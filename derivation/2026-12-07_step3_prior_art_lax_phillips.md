# Step 3 prior art: zeros as states in the lattice scattering system (Dec 7, 2026)

Daniel Toupin / Golden Physics Project, with AI assistance from Grok. This seat: Heart of the Cosmos (GPPDiscovery5).
Follows `2026-12-07_lattice_shadow_unitarity_and_target_pin.md` (Step 3 OPEN: zeros enter as resonances, not states).

## What is already known (prior art, not ours)
- Faddeev–Pavlov (1972) and Lax–Phillips, *Scattering Theory for Automorphic Functions* (Annals of Math. Studies 87, 1976):
  for SL2(Z)\H the scattering matrix is a ratio of completed zetas, its poles are the nontrivial zeros, and the zeros are the
  spectrum of the generator B'' of the compressed semigroup Z''(t) = P+ U(t) P- (cusp-truncated incoming/outgoing spaces).
  Spectrum of B'' = {(ρ − 1)/2}. RH holds iff Z''(t) decays at the rate in Lax–Phillips (6.19).
  Source: Lax, Bull. AMS 2 (1980), "Scattering theory for automorphic functions", §6:
  https://www.ams.org/journals/bull/1980-02-02/S0273-0979-1980-14735-7/S0273-0979-1980-14735-7.pdf
- Lax–Phillips state explicitly: 2B'' + 1/2 is the Hilbert–Pólya operator "all that is missing is an appropriate inner product
  ... which makes (6.20) skew hermitian." Their 1976 appendix "How not to prove the Riemann hypothesis" records a failed route.
- Uetake, "The Lax–Phillips infinitesimal generator and the scattering matrix for automorphic functions" (IMPAN): Theorem 4.4:
  nontrivial zeros = eigenvalues of −2A_c with algebraic multiplicities; RH iff spectrum of 2A_c + I/2 is on the imaginary axis;
  Theorem 6.3: RH iff a vector b_aug is cyclic for A_aug. https://www.impan.pl/shop/publication/transaction/download/product/85177
- Banaszak–Uetake (Amer. J. Math.): adelic version for automorphic L-functions.

## Consequence for our Step 3 — status
- THEOREM (prior art): in the system pinned in Step 2, the zeros ARE states, as eigenvalues of the non-self-adjoint generator of
  the Lax–Phillips semigroup. "Resonance vs state" is already resolved; that is not new and must not be claimed.
- The exact remaining target (RH-equivalent, Lax–Phillips' own formulation): construct an inner product on the scattering space
  K'' in which 2B'' + 1/2 is skew-hermitian (equivalently Z'' is unitary-up-to-decay e^{-t/4}). This is the precise place where
  our arithmetic reflection positivity / unitarity must enter: ARP should supply that inner product.
- OPEN. RH is not claimed. Next: read LP 1976 §7 appendix ("How not to prove RH") so we log its dead end before trying anything.
