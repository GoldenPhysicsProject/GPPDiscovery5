#!/usr/bin/env python3
"""
Verification of (amended per Turbo audit 86c3863e):
  - Theorem 1 (finite-N): Exact number-wavefunction Gram & anticommutator identities
    on l^2(N_M ∩ [2, N]):
      ||R_M^(N) f||^2 = <1_N, G(f) 1_N>,
      <J R_M^(N) f, U J R_M^(N) f> = <1_N, 1/2 {H_num, G(f)} 1_N> - Re<R_M^(N) f, R_M^(N)(U f)>,
    including direct closed-form check G_{n,m}(f) = (nm)^{-1/2} Phi_f(log(m/n)),
    Hermitian-even (Jf = conj(f)) vanishing Re<R_M^(N) f, R_M^(N)(Uf)> = 0,
    and indefinite sign of the double-commutator defect.
  - Theorem 1A, 1(2'), 1(3') (infinite-range W_alpha / W_{-alpha} regularization):
      * Linear divergence of truncated ||R_M^(N) f||^2 as N grows (boundary layer).
      * Z-Poisson exponential decay of |J R_M f(v)| and W_alpha contraction
        ||K_M||_{W_alpha} <= Z_M(1/2 + alpha) < 1 (at alpha = 1.3 for all M >= 0).
      * Exact L^1 / W_alpha-W_{-alpha} pairing identity and critical-line spectral identity
          <R_M f, R_M(Uf)>_{W_a, W_{-a}} = (1/2pi) int |Z_M(1/2+iw)|^2 conj(fhat(-w)) (Uf)hat(-w) dw
        verified via elementary Euler-Maclaurin for Z_M(s) on real-even, complex
        Hermitian-even (Re = 0, Im != 0), non-even pole-neutral, and a one-sided
        pole-neutral falsifier (exact residue -delta_M conj(fhat(-i/2)) (Uf)hat(+i/2)).
  - Theorem 2: Exact (I - K_M) rough-factor log balance identity (shorthand T_cay):
      Q_lag^(M)(f) = T_- + T_mid + T_K + T_cay + Re<R_M f, R_M(U f)>_{W_a, W_{-a}},
    plus the in-regime numerical T_K-necessity witness M=3, a=0.75, f_pn6
    and the support-separated Beurling falsifier B = {3 x 6} + R_3 at a = 0.75 (U_grid = 48.0).

Zero zeta zeros, zero explicit formula, zero RH inputs.

Author / Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
Date: December 21, 2026
"""

import math
import os
import sys
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PREV_DIR = os.path.normpath(
    os.path.join(SCRIPT_DIR, "..", "2026-12-21_l1_rough_tail_balance_identities")
)
sys.path.insert(0, PREV_DIR)
import verify_l1_rough_tail_balance as vlb

V = vlb.V


def zeta_em(s, N=80):
    """Elementary order-8 Euler-Maclaurin evaluation of zeta(s) on integers n >= 1 (zero RH / zero data)."""
    ns = np.arange(1, N, dtype=float)
    val = np.sum(ns ** (-s))
    val += (N ** (1.0 - s)) / (s - 1.0) + 0.5 * (N ** (-s))
    for k, bk in [(2, 1.0 / 6.0), (4, -1.0 / 30.0), (6, 1.0 / 42.0), (8, -1.0 / 30.0)]:
        rf = 1.0
        for j in range(k - 1):
            rf *= (s + j)
        val += (bk / math.factorial(k)) * rf * (N ** (-s - k + 1))
    return val


def Z_M_em(M, s, N=80):
    """Rough-integer Dirichlet series Z_M(s) = prod_{p<=p_M}(1 - p^{-s}) zeta(s) - 1 via Euler-Maclaurin."""
    primes = V.primes_up_to(M)
    prod = 1.0
    for p in primes:
        prod *= (1.0 - p ** (-s))
    return prod * zeta_em(s, N=N) - 1.0


def make_f_herm_pn6(a):
    """Complex Hermitian-even (Jf = conj(f)) pole-neutral C_c^6 witness on [-a, a]."""
    ts = np.linspace(-a, a, 8001)
    w = (1.0 - (ts / a) ** 2) ** 6
    I0 = np.trapezoid(w * np.exp(0.5 * ts), ts)
    I2 = np.trapezoid(w * (ts**2) * np.exp(0.5 * ts), ts)
    c_even = float(I0 / I2)
    J1 = np.trapezoid(w * ts * np.sinh(0.5 * ts), ts)
    J3 = np.trapezoid(w * (ts**3) * np.sinh(0.5 * ts), ts)
    c_odd = float(J1 / J3)

    def f_herm(u, aa=a):
        u = np.asarray(u)
        out = np.zeros(u.shape, dtype=complex)
        m = np.abs(u) < aa
        um = u[m]
        wm = (1.0 - (um / aa) ** 2) ** 6
        fe = wm * (1.0 - c_even * um**2)
        fo = wm * um * (1.0 - c_odd * um**2)
        out[m] = fe + 3.0j * fo
        return out

    return f_herm, c_even, c_odd


def verify_finite_N_gram(label, M, a, func, N_cut=60, is_complex=False):
    """Direct matrix check of G(f), closed form (nm)^{-1/2} Phi_f(log(m/n)), 1/2{H_num, G(f)}, and PSD split."""
    ns = vlb.rough_ints(M, N_cut)
    ns_gt1 = ns[ns > 1]
    ln = np.log(ns_gt1)
    inv_sqrt = 1.0 / np.sqrt(ns_gt1)

    u_hi = math.log(N_cut) + a + 0.5
    u_lo = -a - 0.5
    n_pts = 40001
    u = np.linspace(u_lo, u_hi, n_pts)
    du = u[1] - u[0]

    dtype = complex if is_complex else float
    K = len(ns_gt1)
    B = np.zeros((K, n_pts), dtype=dtype)
    for i, (l_i, w_i) in enumerate(zip(ln, inv_sqrt)):
        B[i] = w_i * func(l_i - u, a)

    G = (np.conj(B) @ B.T) * du
    min_eig = float(np.min(np.linalg.eigvalsh(G)))
    assert min_eig >= -1e-10, f"{label}: Gram matrix not PSD: min_eig={min_eig}"

    # Direct closed-form check: G_{n,m} = (nm)^{-1/2} Phi_f(log(m/n)) where Phi_f(tau) = int conj(f(y)) f(y+tau) dy
    y_grid = np.linspace(-a, a, 16001)
    fy = func(y_grid, a)
    max_cf_err = 0.0
    for i in range(K):
        for j in range(K):
            tau = ln[j] - ln[i]
            if abs(tau) >= 2.0 * a:
                cf = 0.0
            else:
                cf = inv_sqrt[i] * inv_sqrt[j] * np.trapezoid(np.conj(fy) * func(y_grid + tau, a), y_grid)
            err = abs(G[i, j] - cf)
            if err > max_cf_err:
                max_cf_err = float(err)
    assert max_cf_err / max(1.0, float(np.max(np.abs(G)))) < 1e-9, f"{label}: closed-form G_(n,m) mismatch: {max_cf_err}"

    JR_N = np.sum(B, axis=0)
    B_Uf = np.zeros((K, n_pts), dtype=dtype)
    for i, (l_i, w_i) in enumerate(zip(ln, inv_sqrt)):
        x = l_i - u
        B_Uf[i] = w_i * x * func(x, a)
    JRU_N = np.sum(B_Uf, axis=0)

    norm2_direct = float(np.sum(np.abs(JR_N) ** 2) * du)
    norm2_gram = float(np.real(np.sum(G)))
    rel_norm = abs(norm2_direct - norm2_gram) / max(1e-12, norm2_direct)

    U_direct = float(np.sum(u * np.abs(JR_N) ** 2) * du)
    H_half = np.sqrt(ln)
    anticomm = 0.5 * (ln[:, None] + ln[None, :]) * G
    psd_mat = (H_half[:, None] * H_half[None, :]) * G
    odd_corr_c = complex(np.sum(np.conj(JR_N) * JRU_N) * du)
    odd_corr = float(np.real(odd_corr_c))
    U_gram = float(np.real(np.sum(anticomm))) - odd_corr
    rel_U = abs(U_direct - U_gram) / max(1e-12, abs(U_direct))

    E_ac = float(np.real(np.sum(anticomm)))
    E_psd = float(np.real(np.sum(psd_mat)))
    comm_defect = E_ac - E_psd
    assert rel_norm < 1e-12, f"{label}: finite-N Gram norm failed: {rel_norm}"
    assert rel_U < 1e-12, f"{label}: finite-N Gram U-moment failed: {rel_U}"
    print(
        f"FINITE-N GRAM {label:12s} (K={K:2d}) | min_eig={min_eig:+.2e} cf_err={max_cf_err:.2e} | "
        f"rel_norm={rel_norm:.2e} rel_U={rel_U:.2e} | Re(odd)={odd_corr:+.2e} Im(odd)={odd_corr_c.imag:+.2e} | "
        f"E_ac={E_ac:+.4f} E_psd={E_psd:+.4f} comm_def={comm_defect:+.4f}"
    )
    return comm_defect, odd_corr


def verify_weighted_and_spectral():
    """Verify Theorem 1A, 1(2'), 1(3'): truncated blowup, W_alpha contraction, decay, spectral identity + residue."""
    print("=== 3. WEIGHTED W_alpha / W_{-alpha} REGULARITY & CRITICAL-LINE SPECTRAL IDENTITY ===")
    M, a = 3, 0.75
    trunc_norms = []
    for N_cut in [60, 120, 240, 480]:
        ns = vlb.rough_ints(M, N_cut)
        ns_gt1 = ns[ns > 1]
        ln = np.log(ns_gt1)
        inv_sqrt = 1.0 / np.sqrt(ns_gt1)
        u = np.linspace(-a - 0.5, math.log(N_cut) + a + 0.5, 50001)
        du = u[1] - u[0]
        JR_N = np.zeros_like(u)
        for l_i, w_i in zip(ln, inv_sqrt):
            m = np.abs(l_i - u) < a
            JR_N[m] += w_i * V.f_pn6(l_i - u[m], a)
        norm2 = float(np.sum(JR_N**2) * du)
        trunc_norms.append((N_cut, norm2))
    print("  Truncated ||R_3^(N) f_pn6||^2 (linear blowup):", "  ".join(f"N={n}:{v:.2f}" for n, v in trunc_norms))
    assert trunc_norms[-1][1] > 4.0 * trunc_norms[0][1]

    alpha = 1.3
    contr = {m: float(Z_M_em(m, 0.5 + alpha).real) for m in [0, 2, 3, 5]}
    print("  W_alpha contraction Z_M(1/2+1.3):", "  ".join(f"M={m}:{v:.4f}" for m, v in contr.items()))
    assert all(v < 1.0 for v in contr.values())

    ts = np.linspace(-a, a, 4001)
    w_bump = (1.0 - (ts / a) ** 2) ** 6
    K1 = float(np.trapezoid(w_bump * ts * np.exp(0.5 * ts), ts))
    K0 = float(np.trapezoid(w_bump * np.exp(0.5 * ts), ts))
    f_herm, c_even, c_odd = make_f_herm_pn6(a)

    def f_kind(kind, u):
        u = np.asarray(u)
        out = np.zeros(u.shape, dtype=complex)
        m = np.abs(u) < a
        um = u[m]
        wm = (1.0 - (um / a) ** 2) ** 6
        fe = wm * (1.0 - c_even * um**2)
        fo = wm * um * (1.0 - c_odd * um**2)
        if kind == "f_even":
            out[m] = fe
        elif kind == "f_herm":
            out[m] = fe + 3.0j * fo
        elif kind == "f_mixed":
            out[m] = fe + 3.0 * fo
        elif kind == "f_onesided":
            out[m] = wm * (um - K1 / K0)
        return out

    L1 = math.log(5) - a
    V_max = 8.5
    ns = vlb.rough_ints(M, int(math.exp(V_max + a)) + 5)
    ns_gt1 = ns[ns > 1]
    logn = np.log(ns_gt1)
    inv_sqrt = ns_gt1 ** (-0.5)
    vs = np.linspace(L1, V_max, 6001)

    ws = np.linspace(-80.0, 80.0, 3201)
    ZM_sq = np.array([abs(Z_M_em(M, 0.5 + 1j * w, N=80)) ** 2 for w in ws])
    delta_M = float(np.prod([1.0 - 1.0 / p for p in V.primes_up_to(M)]))
    ZM_0 = complex(Z_M_em(M, 0.0, N=80))
    assert abs(ZM_0 + 1.0) < 1e-12

    E = np.exp(1j * np.outer(ws, ts))
    for kind in ["f_even", "f_herm", "f_mixed", "f_onesided"]:
        JRf = np.zeros(len(vs), dtype=complex)
        JRUf = np.zeros(len(vs), dtype=complex)
        for i in range(0, len(vs), 400):
            vc = vs[i:i + 400, None]
            diff = logn[None, :] - vc
            r, c = np.nonzero(np.abs(diff) < a)
            d = diff[r, c]
            fv = f_kind(kind, d) * inv_sqrt[c]
            np.add.at(JRf[i:i + 400], r, fv)
            np.add.at(JRUf[i:i + 400], r, d * fv)
        phys = complex(np.trapezoid(np.conj(JRf) * JRUf, vs))
        tail_max = float(np.max(np.abs(JRf[vs > V_max - 0.5])))

        fv_t = f_kind(kind, ts)
        fhat_neg = np.trapezoid(E * fv_t[None, :], ts, axis=1)
        Ufhat_neg = np.trapezoid(E * (ts * fv_t)[None, :], ts, axis=1)
        spec = complex(np.trapezoid(ZM_sq * np.conj(fhat_neg) * Ufhat_neg, ws) / (2.0 * math.pi))

        fhat_mi2 = complex(np.trapezoid(fv_t * np.exp(-0.5 * ts), ts))
        Ufhat_pi2 = complex(np.trapezoid(ts * fv_t * np.exp(0.5 * ts), ts))
        res_term = delta_M * ZM_0 * np.conj(fhat_mi2) * Ufhat_pi2
        err = abs(phys - (spec + res_term))
        print(
            f"  SPECTRAL {kind:10s} | phys={phys.real:+.6e}{phys.imag:+.6e}j | "
            f"spec+res={(spec+res_term).real:+.6e}{(spec+res_term).imag:+.6e}j | "
            f"err={err:.2e} | tail|JRf|={tail_max:.2e}"
        )
        assert err < 1e-11, f"{kind}: spectral identity mismatch: {err}"
        if kind in ("f_even", "f_herm"):
            assert abs(phys.real) < 1e-12, f"{kind}: Re<R_M f, R_M(Uf)> did not vanish: {phys.real}"
        if kind == "f_herm":
            assert abs(phys.imag) > 1e-3, f"{kind}: expected nonzero imaginary part"
        if kind == "f_onesided":
            assert abs(res_term) > 5e-5, f"{kind}: expected nonzero residue term"
            assert abs(phys - spec) > 5e-5, f"{kind}: expected spectral-only mismatch without residue"
    print("  [PASS] Truncated blowup, W_alpha contraction, exponential decay, critical-line spectral identity, Hermitian-even vanishing, and one-sided residue verified.\n")


def analyze_cayley_case(label, M, a, func, beurling_primes=None, N=1 << 16, U_grid=18.0, v_max=10.5):
    p_next = {2: 3, 3: 5, 5: 7}[M]
    L = a
    L1 = math.log(p_next) - L
    assert 2.0 * L < math.log(p_next)
    du = 2.0 * U_grid / N
    u = np.linspace(-U_grid, U_grid - du, N)
    r_grid = 2.0 * math.pi * np.fft.fftfreq(N, d=du)

    f_vals = func(u, a)
    ps = V.primes_up_to(M) if beurling_primes is None else beurling_primes
    psi = vlb.compute_JM_beurling(f_vals, ps, r_grid, du)

    ns = vlb.rough_ints(M, int(math.exp(v_max + L)) + 5)
    ns_gt1 = ns[ns > 1]
    JRM_f, JRMlog_f = vlb.build_rough_rhs(u, a, func, ns_gt1, v_max)
    JRM_Uf, _ = vlb.build_rough_rhs(u, a, lambda x, aa: x * func(x, aa), ns_gt1, v_max)

    mask_v = (u >= -v_max) & (u <= v_max)
    lhs_U = float(np.sum(u[mask_v] * JRM_f[mask_v] ** 2) * du)
    term_log = float(np.sum(JRMlog_f[mask_v] * JRM_f[mask_v]) * du)
    term_odd = float(np.sum(JRM_f[mask_v] * JRM_Uf[mask_v]) * du)
    rel_U = abs(lhs_U - (term_log - term_odd)) / max(1e-12, abs(lhs_U))

    psi_minus = np.where((u >= -v_max) & (u < -L), psi, 0.0)
    psi_gt = np.where((u >= L1) & (u <= v_max), psi, 0.0)

    R_psi_gt = np.zeros_like(u)
    log_ns = np.log(ns_gt1)
    inv_sqrt = 1.0 / np.sqrt(ns_gt1)
    idx_base = np.where((u >= -L) & (u <= v_max))[0]
    u_base = u[idx_base]
    u0 = u[0]
    for ln_i, w_i in zip(log_ns, inv_sqrt):
        if -L + ln_i > v_max:
            break
        pos = (u_base + ln_i - u0) / du
        i0 = np.floor(pos).astype(int)
        frac = pos - i0
        valid = (i0 >= 0) & (i0 + 1 < N) & ((u_base + ln_i) <= v_max)
        if np.any(valid):
            R_psi_gt[idx_base[valid]] += w_i * (
                (1.0 - frac[valid]) * psi_gt[i0[valid]]
                + frac[valid] * psi_gt[i0[valid] + 1]
            )

    P_mid_R = np.where((u >= -L) & (u < L1), R_psi_gt, 0.0)
    K_psi = np.where((u >= L1) & (u <= v_max), R_psi_gt, 0.0)

    Q_lag = float(np.sum(u * (f_vals**2 + psi**2)) * du)
    Q_lag_v = float(np.sum(u[mask_v] * (f_vals[mask_v] ** 2 + psi[mask_v] ** 2)) * du)
    T_minus = float(np.sum(u * psi_minus**2) * du)
    T_mid = float(np.sum(u * P_mid_R**2) * du)
    T_K = float(np.sum(u * K_psi**2) * du)
    T_cay = float(np.sum(JRMlog_f[mask_v] * (psi_gt[mask_v] - K_psi[mask_v])) * du)
    Q_rec = T_minus + T_mid + T_K + T_cay + term_odd
    abs_err = abs(Q_lag_v - Q_rec)
    rel_Q = abs_err / max(1e-12, abs(Q_lag_v) + abs(lhs_U))

    print(
        f"RF-LOG {label:14s} | rel_U={rel_U:.2e} odd={term_odd:+.2e} | "
        f"Q={Q_lag:+10.4f} abs_err={abs_err:.2e} rec={rel_Q:.2e} | T-={T_minus:+9.4f} "
        f"Tmid={T_mid:+8.4f} TK={T_K:+9.4f} Tcay={T_cay:+10.4f} | T-+Tcay={T_minus+T_cay:+9.4f}"
    )

    assert rel_U < 1e-14, f"{label}: exact U-moment identity failed: {rel_U}"
    if beurling_primes is None:
        assert rel_Q < 1e-3, f"{label}: rough-factor log balance failed: {rel_Q}"
    else:
        assert Q_lag < -15.0, f"{label}: expected negative Beurling Q_lag, got {Q_lag}"
        assert rel_Q > 0.5, f"{label}: expected O(1) balance failure on Beurling, got {rel_Q}"
        assert Q_rec < -30.0, f"{label}: expected negative balance RHS on Beurling, got {Q_rec}"
    return Q_lag, T_minus, T_mid, T_K, T_cay


def main():
    print("=== 1. FINITE-N NUMBER-WAVEFUNCTION GRAM, CLOSED-FORM & HERMITIAN-EVEN CHECKS ===")
    d1, _ = verify_finite_N_gram("M=2 pn6", 2, 0.50, V.f_pn6, N_cut=60)
    d2, _ = verify_finite_N_gram("M=2 mixed", 2, 0.50, vlb.f_mixed_pn6, N_cut=60)
    d3, _ = verify_finite_N_gram("M=3 pn6", 3, 0.75, V.f_pn6, N_cut=60)
    d4, _ = verify_finite_N_gram("M=3 cos w=30", 3, 0.75, lambda u, a: V.f_cos_pn(u, a, 30.0), N_cut=60)
    f_herm, _, _ = make_f_herm_pn6(0.75)
    _, odd_h = verify_finite_N_gram("M=3 herm", 3, 0.75, f_herm, N_cut=60, is_complex=True)
    assert abs(odd_h) < 1e-12, f"Hermitian-even finite-N Re(odd) did not vanish: {odd_h}"
    assert d1 < 0.0 and d4 > 0.0, f"Expected indefinite double-commutator sign: d1={d1}, d4={d4}"
    print("  [PASS] Finite-N Gram PSD, closed-form G_{n,m}, exact anticommutator U-moment (<1e-12), Hermitian-even vanishing, and indefinite double-commutator sign verified.\n")

    print("=== 2. EXACT (I - K_M) ROUGH-FACTOR LOG DECOMPOSITION (7 REAL-PRIME WITNESSES + BEURLING FALSIFIER) ===")
    cases = [
        ("M=2 pn6", 2, 0.50, V.f_pn6, None, 1 << 16, 18.0, 10.5),
        ("M=2 cos w=60", 2, 0.50, lambda u, a: V.f_cos_pn(u, a, 60.0), None, 1 << 16, 18.0, 10.5),
        ("M=2 mixed", 2, 0.50, vlb.f_mixed_pn6, None, 1 << 16, 18.0, 10.5),
        ("M=3 pn6", 3, 0.75, V.f_pn6, None, 1 << 16, 18.0, 10.5),
        ("M=3 cos w=30", 3, 0.75, lambda u, a: V.f_cos_pn(u, a, 30.0), None, 1 << 16, 18.0, 10.5),
        ("M=3 mixed", 3, 0.75, vlb.f_mixed_pn6, None, 1 << 16, 18.0, 10.5),
        ("M=5 pn6", 5, 0.90, V.f_pn6, None, 1 << 16, 18.0, 10.5),
        ("BEURLING 3x6", 3, 0.75, V.f_pn6, [3, 3, 3, 3, 3, 3], 1 << 18, 48.0, 10.5),
    ]
    res_m3 = None
    for c in cases:
        out = analyze_cayley_case(*c)
        if c[0] == "M=3 pn6":
            res_m3 = out
    Q3, Tm3, Tmid3, TK3, Tcay3 = res_m3
    assert Tm3 + Tcay3 < 0.0 and Q3 > 0.0 and TK3 > 0.0
    print(
        f"  [PASS] Numerical T_K-necessity witness verified on M=3 pn6: "
        f"T_- + T_cay = {Tm3 + Tcay3:+.4f} < 0, rescued to Q_lag = {Q3:+.4f} > 0 by T_K + T_mid = {TK3 + Tmid3:+.4f}.\n"
    )

    verify_weighted_and_spectral()
    print("ALL CHECKS AND FALSIFIERS PASSED.")


if __name__ == "__main__":
    main()
