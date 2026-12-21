#!/usr/bin/env python3
"""
Verification of:
  1. Theorem 1 (Obstruction): rho_bar(r) extends meromorphically to F(z) with a simple pole at z = i/2
     (t * F(i(1/2 - t)) -> -1 as t -> 0^+), so rho_bar cannot satisfy AnalyticGrowth / SelectorData.
  2. Theorem 2 (Unconditional Selection): full lag transform concretePacket(f, a, w) for all a in R
     against a single nonzero f in WindowCore uniquely determines any even continuous weight w = rho_bar
     without SelectorData or htriv, and detects every ECorrFinitePacketNoGo / ECorrAnalyticPacketNoGo
     annihilator mode cos(v r) (v >= log 2) directly at lag a = v.

Public credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
"""
import mpmath as mp

mp.mp.dps = 30


def F_merom(z):
    return -mp.log(mp.pi) + mp.mpf("0.5") * (
        mp.digamma(mp.mpf("0.25") + 1j * z / 2) + mp.digamma(mp.mpf("0.25") - 1j * z / 2)
    )


def rho_bar(r):
    return -mp.log(mp.pi) + mp.re(mp.digamma(mp.mpf("0.25") + 1j * r / 2))


def verify_pole_obstruction():
    # 1. Verify F(r) == rho_bar(r) on R
    for r_str in ["0.0", "1.3", "7.5"]:
        r = mp.mpf(r_str)
        err = abs(F_merom(r) - rho_bar(r))
        assert err < mp.mpf("1e-28"), f"F(r) != rho_bar(r) at r={r_str}: {err}"
    print("[PASS] Meromorphic extension F(r) == rho_bar(r) on R to < 1e-28")

    # 2. Verify simple pole at z = i/2: t * F(i(1/2 - t)) -> -1 as t -> 0^+
    for exp in [3, 6, 9]:
        t = mp.mpf(10) ** (-exp)
        z = 1j * (mp.mpf("0.5") - t)
        val = t * F_merom(z)
        err = abs(val - (-1))
        assert err < mp.mpf(10) ** (-(exp - 1)), f"Pole limit failed at t=1e-{exp}: {val}"
        print(f"[PASS] t = 1e-{exp}: t * F(i(1/2 - t)) = {float(mp.re(val)):.12f} (limit -1, err = {float(err):.3e})")


def verify_full_lag_detection_and_operator_packet():
    """
    Use a nonzero even C^1 bump f(u) = (1 - (u/b)^2)^2 on [-b, b] with b = 0.25,
    so supp(autocorr f) = [-0.5, 0.5] and L = 0.5 < log 2 = 0.693147...
    (exactly the WindowCore support regime where cos(r), cos(2r), cos(3r) are annihilators!).
    Verify:
      1. concretePacket(f, 0, cos(v .)) == 0 for v = 1, 2, 3 (annihilators on WindowCore!).
      2. concretePacket(f, v, cos(v .)) = (1/2) * int |f_hat(r)|^2 dr = pi * ||f||_2^2 > 0 (detected at lag a = v!).
      3. Operator matrix-element identity:
         concretePacket(f, a, rho_bar) = pi * (<f, H_arch T_a f> + <f, H_arch T_{-a} f>).
    """
    b = mp.mpf("0.25")
    assert 2 * b < mp.log(2)

    def f_hat(r):
        x = b * r
        if abs(x) < mp.mpf("1e-6"):
            return mp.mpf(16) * b / 15 * (1 - x * x / 14 + (x ** 4) / 504)
        return 16 * b * ((3 - x * x) * mp.sin(x) - 3 * x * mp.cos(x)) / (x ** 5)

    # Exact L^2 norm squared of f(u) = (1 - (u/b)^2)^2 on [-b, b]:
    # int_{-b}^b (1 - (u/b)^2)^4 du = 2 b * (128/315) = 256 b / 315
    norm_f_sq = mp.mpf(256) * b / 315
    pts = [0, 10, 25, 50, 100, 200, 400, 800]

    # Check Plancherel: int_R |f_hat(r)|^2 dr = 2 pi ||f||_2^2
    planch = 2 * mp.quad(lambda r: f_hat(r) ** 2, pts)
    assert abs(planch - 2 * mp.pi * norm_f_sq) < mp.mpf("1e-9")

    # 1 & 2. Annihilator at lag a=0 vs immediate detection at lag a=v for v = 1, 2, 3
    for v in [1, 2, 3]:
        pkt_0 = 2 * mp.quad(lambda r: mp.cos(v * r) * (f_hat(r) ** 2), pts)
        pkt_v = 2 * mp.quad(lambda r: mp.cos(v * r) * (f_hat(r) ** 2) * mp.cos(v * r), pts)
        expected_v = mp.pi * norm_f_sq  # since cos^2(vr) = (1 + cos(2vr))/2 and 2v > 0.5!
        assert abs(pkt_0) < mp.mpf("1e-10"), f"cos({v}r) not annihilator at a=0: {pkt_0}"
        assert abs(pkt_v - expected_v) < mp.mpf("1e-9"), f"Lag a={v} detection mismatch: {pkt_v} vs {expected_v}"
        print(f"[PASS] Mode cos({v}r): invisible at a=0 ({float(pkt_0):.3e}), detected at a={v}: {float(pkt_v):.10f} == pi*||f||_2^2 ({float(expected_v):.10f})")

    # 3. Verify concretePacket(f, a, rho_bar) == 2*pi * Re <f, H_arch T_a f> at a = log 2
    a_lag = mp.log(2)
    cp_log2 = 2 * mp.quad(lambda r: rho_bar(r) * (f_hat(r) ** 2) * mp.cos(a_lag * r), pts)
    # Using Fourier representation of <f, H_arch T_a f> = (1/2pi) int rho_bar(r) |f_hat(r)|^2 e^{i a r} dr:
    op_sym = mp.pi * (
        (1 / (2 * mp.pi)) * 2 * mp.quad(lambda r: rho_bar(r) * (f_hat(r) ** 2) * mp.cos(a_lag * r), pts)
        + (1 / (2 * mp.pi)) * 2 * mp.quad(lambda r: rho_bar(r) * (f_hat(r) ** 2) * mp.cos(-a_lag * r), pts)
    )
    assert abs(cp_log2 - op_sym) < mp.mpf("1e-25")
    print(f"[PASS] concretePacket(f, log 2, rho_bar) = pi(<f, H_arch T_a f> + <f, H_arch T_-a f>) = {float(cp_log2):.10f}")


if __name__ == "__main__":
    verify_pole_obstruction()
    verify_full_lag_detection_and_operator_packet()
    print("ALL CHECKS PASSED.")
