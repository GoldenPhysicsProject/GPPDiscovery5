"""Sanity check (NUMERICAL) of Theorem A of derivation/2026-12-10_drive_tex_survey.md.
Hardy space on the unit circle (a model of the half-plane Hankel picture).
K = H^2_+ (z^k, k>=0), L_phi = phi^{-1} * H^2_- . Hankel H_phi = P_- M_phi P_+ ; mu_n = 1 - s_n^2 with s_n = sing. values of
P_{L} P_{K}.  Claim: for h, 1/h in H^infty (outer), symbol phi*(hbar/h) or phi*(h/hbar) gives
mu_n(new) / mu_n(old) in [kappa^-2, kappa^2], kappa = ||h||_inf ||1/h||_inf.
We use a symbol with a high winding (many near-1 singular values): phi = z^{-m} * B(z)-like unimodular smooth phase."""
import numpy as np
M = 1<<14                      # FFT grid on circle
th = 2*np.pi*np.arange(M)/M
z = np.exp(1j*th)
def hankel_sv(sym, N=120, shift=0):
    # symbol coefficients c_k = (1/M) sum sym e^{-ik th}; Hankel matrix entries c_{-(i+j+1)} (i,j>=0): maps H2_+ -> H2_-
    c = np.fft.fft(sym)/M       # c[k] for k mod M
    idx = -(np.arange(N)[:,None]+np.arange(N)[None,:]+1)
    H = c[idx % M]
    return np.linalg.svd(H, compute_uv=False)
m = 0
A = 11.0
# unimodular symbol with winding: phi = z^{-m} e^{i 3 sin(th)} -> many singular values near 1 for the Hankel P_- M_phi P_+ (phi ~ z^{-m} puts m modes into H2_-)
phi = z**(-m)*np.exp(1j*A*np.sin(th))
s0 = hankel_sv(phi)
mu0 = 1-s0**2
print("baseline mu_n (first 30):", np.array2string(mu0[:8],precision=2))
for a in [0.2,0.5,0.7071,0.9]:
    for kind in ['hbar/h','h/hbar']:
        h = 1 - a*z        # outer, invertible, analytic in the disc
        u = (np.conj(h)/h) if kind=='hbar/h' else (h/np.conj(h))
        s1 = hankel_sv(phi*u); mu1 = 1-s1**2
        kappa = (1+a)/(1-a)
        sel = mu0>1e-10
        r = mu1[sel]/mu0[sel]
        ok = (r.max() <= kappa**2*(1+1e-9)) and (r.min() >= kappa**-2*(1-1e-9))
        print(f"a={a:.4f} {kind:7s} kappa^2={kappa**2:8.3f}  ratio mu_new/mu_old over {sel.sum()} indices with mu_old>1e-9: min {r.min():.3f} max {r.max():.3f}  within [k^-2,k^2]: {ok}")
