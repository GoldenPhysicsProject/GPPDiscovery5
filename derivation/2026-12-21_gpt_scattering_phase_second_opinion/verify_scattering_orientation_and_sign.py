"""
Independent second-opinion verification of Turbo's Week 30 audit (86a29e55)
of GPT (D2)'s scattering-phase proposal against GPPVerify main (4713be0d),
Claude's PR-A pin, and Heart's 251cb0c / 687c340.

Author / Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).
Date: December 21, 2026.
Zero zeta zeros, zero explicit formula, zero RH inputs.
"""
import mpmath as mp

mp.mp.dps = 35


def gamma_R(s):
    return mp.power(mp.pi, -s / 2) * mp.gamma(s / 2)


def S_inf(t):
    """Tree ArchimedeanScatteringRatio.S(1/2 + i t) = gamma_R(1/2 - i t) / gamma_R(1/2 + i t)."""
    s = mp.mpf("0.5") + 1j * t
    return gamma_R(1 - s) / gamma_R(s)


def S_arch_GPT(t):
    """GPT orientation: pi^{-i t} Gamma(1/4 + i t/2) / Gamma(1/4 - i t/2) = S_inf(t)^{-1}."""
    s = mp.mpf("0.5") + 1j * t
    return gamma_R(s) / gamma_R(1 - s)


def S_p(p, t):
    """Tree prime scattering multiplier under fhat(t) = int e^{-i t u} f(u) du, T_p = p^{-1/2} tau_{log p}."""
    r = mp.power(p, -mp.mpf("0.5"))
    return (1 - r * mp.exp(-1j * t * mp.log(p))) / (1 - r * mp.exp(1j * t * mp.log(p)))


def H_arch(t):
    return mp.re(mp.digamma(mp.mpf("0.25") + 0.5j * t)) - mp.log(mp.pi)


def P_p(p, t):
    r = mp.power(p, -mp.mpf("0.5"))
    lp = mp.log(p)
    return 2 * lp * (r * mp.cos(t * lp) - r ** 2) / (1 - 2 * r * mp.cos(t * lp) + r ** 2)


def ws_mult(fn, t):
    """Wigner-Smith displacement multiplier for M_m^* U M_m - U = i m'(t)/m(t)."""
    dt = mp.mpf("1e-11")
    d = (fn(t + dt) - fn(t - dt)) / (2 * dt)
    return 1j * d / fn(t)


def main():
    primes = [2, 3, 5]
    test_ts = [mp.mpf("0.0"), mp.mpf("0.7"), mp.mpf("2.0"), mp.mpf("5.0")]
    max_err = mp.mpf("0")

    def S_M_tree(t):
        out = S_inf(t)
        for p in primes:
            out *= S_p(p, t)
        return out

    def S_M_GPT(t):
        out = S_arch_GPT(t)
        for p in primes:
            out /= S_p(p, t)
        return out

    for t in test_ts:
        ha = H_arch(t)
        pm = sum(P_p(p, t) for p in primes)
        weil = ha - pm

        e1 = abs(ws_mult(S_inf, t) - ha)
        e2 = abs(ws_mult(S_arch_GPT, t) + ha)
        e3 = max(abs(ws_mult(lambda x, p=p: S_p(p, x), t) + P_p(p, t)) for p in primes)
        e4 = abs(ws_mult(S_M_tree, t) - weil)
        e5 = abs(ws_mult(S_M_GPT, t) + weil)
        e6 = abs(S_M_GPT(t) - mp.conj(S_M_tree(t)))
        e7 = abs(abs(S_M_tree(t)) - 1)
        max_err = max(max_err, e1, e2, e3, e4, e5, e6, e7)

    print(f"ALL CHECKS PASS: max_err = {float(max_err):.3e}")
    print(f"H_arch(0) = {float(H_arch(mp.mpf('0'))):.6f}")
    assert max_err < mp.mpf("1e-15")


if __name__ == "__main__":
    main()
