import math
import cmath
import numpy as np

def is_prime(n):
    if n < 2:
        return False
    for d in range(2, int(n**0.5) + 1):
        if n % d == 0:
            return False
    return True

def von_mangoldt(n):
    if n < 2:
        return 0.0
    for p in range(2, n + 1):
        if is_prime(p):
            m = n
            while m % p == 0:
                m //= p
            if m == 1:
                return math.log(p)
    return 0.0

# Test function f in WindowCoreAt L: smooth bump supported on [-L/2, L/2]
# Pick f(x) = cos^2(pi x / L) on [-L/2, L/2], 0 outside (C^1, fast Fourier decay)
L = 2.5
P_cut = int(math.floor(math.exp(L)))  # floor(e^2.5) = 12
primes_L = [p for p in range(2, P_cut + 1) if is_prime(p)]

# Compute autocorrelation a_f(v) = int f(x) f(x - v) dx numerically (exact to ~1e-15)
dx = 1e-4
xs = np.arange(-L/2, L/2 + dx/2, dx)
fx = np.cos(math.pi * xs / L) ** 2

def a_f(v):
    av = abs(v)
    if av >= L:
        return 0.0
    # integral over [-L/2 + av, L/2] of f(x) f(x - av) dx
    u = np.linspace(-L/2 + av, L/2, 4001)
    vals = (np.cos(math.pi * u / L) ** 2) * (np.cos(math.pi * (u - av) / L) ** 2)
    return float(np.trapezoid(vals, u))

# Exact Fourier transform f_hat(t) = int_{-L/2}^{L/2} cos^2(pi x / L) e^{-i t x} dx
# cos^2(pi x / L) = 1/2 + (1/2) cos(2 pi x / L)
# int_{-L/2}^{L/2} e^{-i t x} dx = L * sinc(t L / (2 pi))  [where sinc(u) = sin(pi u)/(pi u)]
def f_hat(t):
    u = t * L / (2.0 * math.pi)
    return 0.5 * L * (np.sinc(u) + 0.5 * np.sinc(u - 1.0) + 0.5 * np.sinc(u + 1.0))

# 1. Exact PrimePart(Qlag(N, f)) for N = 50 >= floor(e^L) = 12
N = 50
prime_part_qlag = sum(
    (von_mangoldt(n) / math.sqrt(n)) * (a_f(math.log(n)) + a_f(-math.log(n)))
    for n in range(1, N + 1)
)

# 2. Finite-dimensional TFD Parity Sewing Determinant D_L(t) = det(I - oplus_{p <= floor(e^L)} p^{-1/4 + it/2} S)
# Note: det(I_2 - x S) = 1 - x^2, so for x_p(t) = p^{-1/4 + it/2}, x_p(t)^2 = p^{-1/2 + it}.
# Spectral shift density: 2 * Re(i * d/dt log D_L(t)) = -2 * d/dt arg D_L(t)
def log_D_L(t):
    # Compute directly via 2x2 matrix determinants for each prime p in primes_L
    total = 0j
    S = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    for p in primes_L:
        x_p = p ** (-0.25 + 0.5j * t)
        det_p = np.linalg.det(I2 - x_p * S)
        total += cmath.log(det_p)
    return total

def spectral_shift_density(t, h=1e-6):
    # Analytic derivative: sum_p (log p) * p^{-1/2 + it} / (1 - p^{-1/2 + it})
    analytic = sum(
        math.log(p) * (p ** (-0.5 + 1j * t)) / (1.0 - p ** (-0.5 + 1j * t))
        for p in primes_L
    )
    # Finite-difference check on actual 2x2 matrix determinants
    fd = 1j * (log_D_L(t + h) - log_D_L(t - h)) / (2.0 * h)
    return 2.0 * analytic.real, 2.0 * fd.real

# Check determinant derivative identity at several t values
max_det_err = max(
    abs(spectral_shift_density(t)[0] - spectral_shift_density(t)[1])
    for t in [0.0, 0.7, 2.3, 5.1, 11.4]
)

# 3. Integrate (1 / 2pi) int_{-T}^{T} |f_hat(t)|^2 * 2 Re(i d/dt log D_L(t)) dt
T = 80.0
M_grid = 160001
ts = np.linspace(-T, T, M_grid)
fh2 = np.array([f_hat(t)**2 for t in ts])
# Vectorized analytic density from D_L(t)
rho = np.zeros_like(ts)
for p in primes_L:
    z = (p ** (-0.5)) * np.exp(1j * ts * math.log(p))
    rho += 2.0 * math.log(p) * np.real(z / (1.0 - z))

det_integral = float(np.trapezoid(fh2 * rho, ts) / (2.0 * math.pi))

# 4. Also verify M_tau twist: D_L(t + tau) reproduces 2 (Lambda(n)/sqrt(n)) cos(tau log n) a_f(log n)
tau = 1.2345
rho_tau = np.zeros_like(ts)
for p in primes_L:
    z = (p ** (-0.5)) * np.exp(1j * (ts + tau) * math.log(p))
    rho_tau += 2.0 * math.log(p) * np.real(z / (1.0 - z))
det_integral_tau = float(np.trapezoid(fh2 * rho_tau, ts) / (2.0 * math.pi))
qlag_tau = sum(
    2.0 * (von_mangoldt(n) / math.sqrt(n)) * math.cos(tau * math.log(n)) * a_f(math.log(n))
    for n in range(1, N + 1)
)

# 5. Single-prime TFD correlator check: <[H, C_p] C_p^{m-1} x C_p^m>_{Omega_p} = Lambda(p^m) / sqrt(p^m)
tfd_err = 0.0
for p in primes_L:
    q = 1.0 / p
    # Truncate Fock sum at K=120 (p^{-120} < 1e-36)
    amps = [math.sqrt(1.0 - q) * (q ** (k / 2.0)) for k in range(150)]
    for m in range(1, 5):
        if p ** m <= P_cut:
            corr = sum(math.log(p) * amps[k] * amps[k + m] for k in range(150 - m))
            target = von_mangoldt(p ** m) / math.sqrt(p ** m)
            tfd_err = max(tfd_err, abs(corr - target))

print(f"L = {L}, floor(e^L) = {P_cut}, primes_L = {primes_L} (matrix size = {2*len(primes_L)}x{2*len(primes_L)})")
print(f"1. 2x2 Matrix det log-derivative max error   = {max_det_err:.3e}")
print(f"2. PrimePart(Qlag(N={N}, f))                 = {prime_part_qlag:.12f}")
print(f"   (1/2pi) int |f_hat(t)|^2 * (-2 d/dt arg D_L) = {det_integral:.12f}")
print(f"   Exact discrepancy                         = {abs(prime_part_qlag - det_integral):.3e}")
print(f"3. M_tau (tau={tau}) Qlag                    = {qlag_tau:.12f}")
print(f"   M_tau via shifted D_L(t + tau)            = {det_integral_tau:.12f}")
print(f"   Exact discrepancy                         = {abs(qlag_tau - det_integral_tau):.3e}")
print(f"4. TFD correlator <[H,C_p]C_p^(m-1) x C_p^m> max error = {tfd_err:.3e}")
