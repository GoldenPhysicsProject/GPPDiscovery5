# Spectral content of Q_lattice: the zeros as spectral lines seen from the edge (Dec 8, 2026)

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).

Source: GPPVerify LatticeEdgeAssembly (#792). QLattice g = Re lim_{σ→0+} (1/2π) ∫ ĝ(τ) [D_σ(τ) + 2σ/(σ²+τ²)] dτ, where D_σ(τ) = Λ'/Λ(1+σ+iτ) + Λ'/Λ(1+σ−iτ) (Λ = completed zeta).

## 1. Hadamard expansion (CHECKED, standard)
Λ'/Λ(s) = Σ_ρ 1/(s−ρ) − 1/s − 1/(s−1) (zeros summed in symmetric pairs).
The −1/(s−1) term at s = 1+σ±iτ is exactly cancelled by the pole compensator 2σ/(σ²+τ²). So the in-tree poleComp is the pole of Λ at 1.
For ρ = β+iγ and s = 1+iτ: Re 1/(s−ρ) = (1−β)/((1−β)² + (τ−γ)²) = π·P_{1−β}(τ−γ), a Lorentzian (Poisson kernel) of width 1−β centred at γ.

## 2. What Q_lattice is
Q_lattice g = (zero sum of ĝ smeared by Lorentzians) + (the −1/s term).
- Each zero is a **spectral line** at height γ with **width 1−β**, its distance to the edge Re s = 1.
- The mirror twin 1−ρ̄ = (1−β)+iγ gives width β. **The twin widths always add up to 1** (conserved by the fold). A line zero splits it equally, ½ + ½.
- The fold weight e^{−|u|/2} (ExpAbsFourier #787) has Fourier transform a Lorentzian of width exactly ½.
So: **RH ⇔ every spectral line in Q_lattice has the fold's natural width ½.** CHECKED (from §1). This is the same equal-widths statement as the Lax–Phillips resonance reading, now inside our own Lean objects.

## 3. Consequence for the identity route
The order-2 assembly weilForm(foldMap g) = Q_lattice g + ∫ g e^{−|u|} is a true identity (PROVED in Lean). But its right side is **the zero side viewed from the edge**, not an independent list of centred states. So it cannot by itself supply the "right-hand list" needed by measure uniqueness (note 2026-12-08_scattering_widths_and_identity_route §4).
**Verdict:** e_corr as built is the explicit formula, an exact identity, and correct; but the independent centred list must come from a different source. That source must be a spectrum known **a priori** to be centred (a self-adjoint or unitary realization whose states are the zeros). This is statehood, `ArithmeticPhysicsCorrespondence`. OPEN.

## 4. The sharpened target in Daniel's language
Each zero is a spectral line; the mirror conserves total width 1 between twins. A line can split its width unequally (β vs 1−β) only as a tunneling, entangled twin pair. RH ⇔ no line ever splits unequally ⇔ every line is a single self-mirrored state of width ½.
Next (OPEN): look for a realization where the width is a **quantum number fixed by the representation** (e.g. the principal-series Casimir fixing Re Δ), not a dynamical quantity. That would make width ½ an identity.

Labels: §1 CHECKED, §2 CHECKED, §3 PROVED (Lean identity) + verdict, §4 OPEN.
