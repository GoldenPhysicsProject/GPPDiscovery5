import numpy as np

def neg(X):
    return int(np.sum(np.linalg.eigvalsh((X + X.T) / 2) < -1e-8)) if X.size else 0

rng = np.random.default_rng(31)
count = 0
for trial in range(300):
    n = 7
    k0 = trial % 3
    m = 1 + trial % 3
    lam = np.array([-2.0, -1.0, 0.0, 0.0, 1.0, 2.0, 3.0])
    lam[2:4] = 1.5
    lam[2:2+k0] = 0
    Q = np.diag(lam)
    P0 = np.diag((lam == 0).astype(float))
    A = rng.normal(size=(n, m))
    mode = (trial // 3) % 3
    if mode == 0:
        A = (np.eye(n) - P0) @ A
    elif mode == 1 and k0:
        # Force all columns to share one kernel direction.
        A[2:4] = np.outer(np.ones(2), rng.normal(size=m))
    _, _, vt = np.linalg.svd(A.T)
    ker = vt[m:].T
    Br = A.T @ np.linalg.pinv(Q) @ A
    C = P0 @ A
    _, sc, vtc = np.linalg.svd(C)
    r = int(np.sum(sc > 1e-8))
    Y = vtc[r:].T
    def npos(X):
        return neg(-X)
    predicted = neg(Q) - m + r + npos(Y.T @ Br @ Y)
    actual = neg(ker.T @ Q @ ker)
    assert predicted == actual, (trial, predicted, actual)
    Z = rng.normal(size=(m, m))
    M = Z @ Z.T + .2*np.eye(m)
    predicted_h = neg(Q) - m + r + npos(Y.T @ (Br + np.linalg.inv(M)) @ Y)
    actual_h = neg(Q + A @ M @ A.T)
    assert predicted_h == actual_h, (trial, predicted_h, actual_h)
    count += 1
print(f"inertia and Haynsworth: {count}/{count} singular and nonsingular cases agree")

from scipy.integrate import quad
from scipy.special import digamma

for r in [0.0, 0.7, 5.0, 20.0]:
    f = lambda u: -.75 if u == 0 else (np.exp(-2*u)-np.exp(-u/2)*np.cos(r*u)) / (-np.expm1(-2*u))
    val = sum(quad(f, j/4, (j+1)/4, epsabs=1e-12, epsrel=1e-12)[0] for j in range(320))
    lhs = -(np.euler_gamma+np.log(np.pi)) + 2*val
    rhs = np.real(digamma(.25 + .5j*r)) - np.log(np.pi)
    diff = abs(lhs-rhs)
    assert diff < 1e-9
    print(f"archimedean r={r}: difference={diff:.3e}")
