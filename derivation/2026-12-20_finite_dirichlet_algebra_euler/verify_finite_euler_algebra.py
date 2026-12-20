import math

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

# Truncated Dirichlet convolution algebra A_L of dimension M = floor(e^L):
# Vectors indexed 1..M; (a * b)(n) = sum_{d | n} a(d) b(n/d) for n <= M.
def conv(a, b, M):
    out = [0.0] * (M + 1)
    for i in range(1, M + 1):
        if a[i] == 0.0:
            continue
        ai = a[i]
        for j in range(1, M // i + 1):
            if b[j] != 0.0:
                out[i * j] += ai * b[j]
    return out

def H_deriv(a, M):
    out = [0.0] * (M + 1)
    for n in range(1, M + 1):
        out[n] = math.log(n) * a[n]
    return out

for L in [2.5, 4.0]:
    M = int(math.floor(math.exp(L)))
    primes_M = [p for p in range(2, M + 1) if is_prime(p)]

    # 1. Global comb 1_{A_L}
    one = [0.0] + [1.0] * M

    # 2. Finite Euler product prod_{p <= M}^* (delta_1 - delta_p) = mu_{A_L}
    mu_prod = [0.0] * (M + 1)
    mu_prod[1] = 1.0
    for p in primes_M:
        fac = [0.0] * (M + 1)
        fac[1] = 1.0
        fac[p] = -1.0
        mu_prod = conv(mu_prod, fac, M)

    # 3. Finite Euler product prod_{p <= M}^* (1_{p^N}) = 1_{A_L}
    euler_one = [0.0] * (M + 1)
    euler_one[1] = 1.0
    for p in primes_M:
        fac = [0.0] * (M + 1)
        pk = 1
        while pk <= M:
            fac[pk] = 1.0
            pk *= p
        euler_one = conv(euler_one, fac, M)

    # Check 1_{A_L} * mu_prod == delta_1 and euler_one == 1_{A_L}
    id_chk = conv(one, mu_prod, M)
    delta1 = [0.0] * (M + 1); delta1[1] = 1.0
    inv_err = max(abs(id_chk[n] - delta1[n]) for n in range(1, M + 1))
    euler_err = max(abs(euler_one[n] - one[n]) for n in range(1, M + 1))

    # 4. Global algebraic logarithmic derivative: H(1_{A_L}) * (1_{A_L})^{-1} == Lambda_{A_L}
    log_deriv = conv(H_deriv(one, M), mu_prod, M)
    lam_err = max(abs(log_deriv[n] - von_mangoldt(n)) for n in range(1, M + 1))

    # 5. Leibniz derivation check on A_L: H(a * b) == H(a) * b + a * H(b)
    lhs = H_deriv(conv(one, one, M), M)
    rhs = [conv(H_deriv(one, M), one, M)[n] + conv(one, H_deriv(one, M), M)[n] for n in range(M + 1)]
    leib_err = max(abs(lhs[n] - rhs[n]) for n in range(1, M + 1))

    print(f"L={L} (M=floor(e^L)={M}, |primes|={len(primes_M)}):")
    print(f"  ||1_{{A_L}} * prod(delta_1 - delta_p) - delta_1||_inf = {inv_err:.3e}")
    print(f"  ||prod(1_{{p^N}}) - 1_{{A_L}}||_inf                   = {euler_err:.3e}")
    print(f"  ||H(1_{{A_L}}) * 1_{{A_L}}^{{-1}} - Lambda_{{A_L}}||_inf    = {lam_err:.3e}")
    print(f"  ||H(1*1) - (H(1)*1 + 1*H(1))||_inf                  = {leib_err:.3e}")
