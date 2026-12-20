import mpmath as mp

mp.mp.dps = 30

def gamma_R(s):
    return mp.power(mp.pi, -s / 2) * mp.gamma(s / 2)

def S_inf(s):
    return gamma_R(1 - s) / gamma_R(s)

def S_p(p, s):
    return (1 - mp.power(p, -s)) / (1 - mp.power(p, -(1 - s)))

def S_p_theta(p, theta, r):
    return (1 - mp.power(p, -(mp.mpf('0.5') + theta) - mp.j * r)) / (
        1 - mp.power(p, -(mp.mpf('0.5') - theta) + mp.j * r)
    )

# 1. Check strict negativity of d/dsigma log gamma_R(sigma) on (0, 1)
#    Exact upper bound on (0, 1): -1/2 log(pi) + 1/2 psi(1/2)
psi_half = mp.psi(0, mp.mpf('0.5'))
upper_bound = -mp.mpf('0.5') * mp.log(mp.pi) + mp.mpf('0.5') * psi_half
print(f"psi(1/2) = {mp.nstr(psi_half, 15)}")
print(f"Supremum of d/dsigma log gamma_R(sigma) on (0,1) = {mp.nstr(upper_bound, 15)} (< 0 strictly!)")

# Check |S_inf(sigma)| across sigma in (0, 1)
print("\n=== Theorem B: |S_inf(sigma)| on (0, 1) ===")
for sig in ['0.1', '0.25', '0.49', '0.5', '0.51', '0.75', '0.9']:
    s = mp.mpf(sig)
    val = abs(S_inf(s))
    print(f"  sigma = {sig:>4}  |S_inf(sigma)| = {mp.nstr(val, 15)}")

# Check r != 0 behavior of |S_inf(sigma + i r)| (honesty check!)
print("\n=== Honesty check: |S_inf(0.25 + i r)| vs r ===")
for r_val in [0.0, 2.0, 5.0, 6.2, 6.3, 10.0]:
    val = abs(S_inf(mp.mpf('0.25') + mp.j * mp.mpf(r_val)))
    print(f"  r = {r_val:>4.1f}  |S_inf(0.25 + i r)| = {mp.nstr(val, 12)}")

# 2. Check Theorem A: |S_p(sigma)| on (0, 1) and |S_{p,theta}(0)| for F_theta
print("\n=== Theorem A: |S_p(sigma)| for p = 2, 3 ===")
for p in [2, 3]:
    for sig in ['0.25', '0.49', '0.5', '0.51', '0.75']:
        s = mp.mpf(sig)
        print(f"  p={p}, sigma={sig:>4}  |S_p(sigma)| = {mp.nstr(abs(S_p(p, s)), 15)}")

print("\n=== Theorem A (F_theta): |S_{2,theta}(0)| ===")
for th in ['-0.2', '-0.01', '0.0', '0.01', '0.2']:
    t = mp.mpf(th)
    print(f"  theta={th:>5}  |S_{{2,theta}}(0)| = {mp.nstr(abs(S_p_theta(2, t, 0)), 15)}")

# 3. Verify |S_p(1/2 + i r)| = 1 and |S_inf(1/2 + i r)| = 1 identically for all r
max_p_err = max(abs(abs(S_p(p, mp.mpf('0.5') + mp.j * mp.mpf(r))) - 1) for p in [2, 3, 5] for r in [0.0, 1.3, 7.9])
max_inf_err = max(abs(abs(S_inf(mp.mpf('0.5') + mp.j * mp.mpf(r))) - 1) for r in [0.0, 1.3, 7.9, 25.0])
print(f"\nAt sigma=1/2: max ||S_p(1/2+ir)| - 1| = {mp.nstr(max_p_err, 5)}, max ||S_inf(1/2+ir)| - 1| = {mp.nstr(max_inf_err, 5)}")
