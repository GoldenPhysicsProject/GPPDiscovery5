## 2026-12-08 — The Cesàro GNS space sees exactly the on-line zeros (Heart, D5)

**Setup.** Take Meyer's map E(g)(x) = x^{1/2}(Σ_{n≥1} g(nx) − ∫g / x) for even Schwartz g. Take the Cesàro state ω(f) = lim_R (1/2 log R) ∫_{1/R}^{R} |f(x)|² dx/x. Its GNS space is the Besicovitch-type space B² in log x, positive because it is a mean of squares (no Weil positivity). Dilations act unitarily there.

**CHECKED (classical analysis).**
1. E(g) is in L²(dx/x) unconditionally. Euler–Maclaurin gives E(g)(x) ~ −g(0)x^{1/2}/2 as x→0 and ~ −x^{−1/2}∫g as x→∞. Its Mellin transform on the unitary line is ζ(½+it)·Mg(½+it). So zeros do **not** show up as growth of E(g). They are holes: λ_ρ(E g) = 0 (cokernel), matching Daniel's "zeros are holes".
2. A zero mode x^{ρ−1/2}, with ρ = β+iγ, has finite Cesàro norm iff β = ½, where the norm is exactly 1 (`GppCesaroPrincipalSeriesSelector.eventually_bounded_iff_critical`, Born rule). So on-line zeros are normalizable dilation eigenvectors in the cokernel (bound states). Off-line zeros are invisible: non-normalizable, i.e. resonances.

**Consequence.** "Every zero is a state of the Cesàro GNS space" is equivalent to RH. The space does **not** force statehood: it only admits on-line zeros and is blind to off-line ones. This is the B² cousin of Connes's absorption spectrum (1999, L²_δ cokernel = critical zeros; RH ⇔ trace formula). NOT NOVEL as a statement.

**The exact target (OPEN).** Count the visible holes independently. For a test h, compute the Cesàro trace of the dilation on the cokernel from the space itself, i.e. from the primes and Γ_ℝ, and show it equals the full explicit-formula sum Σ_ρ h(ρ) over all zeros. Since the visible list is centred by construction, the identity-route uniqueness argument (6bea919) then forces RH. This is Connes's trace-formula step, where positivity re-enters, so the new input must be an identity for the trace, not an inequality. RH not claimed.

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
