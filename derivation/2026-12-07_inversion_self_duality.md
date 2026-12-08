# Inversion self-duality: the line is where a state equals its own hologram (Dec 7, 2026)

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
Daniel's picture: inside and outside of the circle are holograms of what is on it, related by sphere inversion.

## PROVED (Lean, GPPVerify PR #786, `InversionSelfDual.lean`)
J f(x) = x⁻¹ · conj f(1/x) on the positive half-line (the d = 1 radial-quantization conjugation; inside x < 1 ↔ outside x > 1).
- `J_J`: J is an involution.
- `J_prim`: J sends the primary x^{−Δ} to x^{−(1 − conj Δ)}: inversion IS the antiunitary shadow Δ ↦ 1 − Δ̄.
- `prim_selfDual_iff`: x^{−Δ} is J-self-dual ⇔ Re Δ = 1/2.
(J is also L²(dx)-norm preserving: ∫|x⁻¹ f(1/x)|² dx = ∫|f|²; not yet in Lean.)
Geometry is always self-dual; a state is self-dual exactly on the line.

## Target (OPEN), sharpened
Via y = s/(1−s), y ↦ 1/y is s ↦ 1 − s, and on the modular axis it is S. The folded zero mode F_ρ is S-invariant
(PROVED, modularity). Target: F_ρ is J-self-dual, i.e. it equals its own hologram including the conjugation. By
`prim_selfDual_iff` this puts Δ = ρ on the line. What modularity gives is invariance without the conjugation; the missing
input is the reality of the mode (conj F_ρ matched to F_ρ). RH not claimed.

## WWIF form of the target (Daniel, Dec 7): exact restatement, not a proof
Zero quadruplet {ρ, ρ̄, 1−ρ, 1−ρ̄} = lifts {++, −−, −+, +−}. On the line the anti-aligned pair falls onto the aligned pair
(1−ρ̄ = ρ, 1−ρ = ρ̄): four lifts collapse to two, and only χ = ± is visible. RH ⇔ no zero ever shows its hidden lift label.

## Primes live on the circle (CHECKED, elementary)
On Re s = ½ each prime enters as p^{−s} = p^{−1/2}·e^{−it log p}: fixed size, pure phase. The primes act as rotations p^{it},
which preserve length only on the line. So "primes are phases on the circle" is the statehood lemma's norm-preserving flow.
Next (OPEN): the space where all primes rotate together (prior art: Connes' scaling action on the adele class space); show
the zero modes are its states, and then the line follows.
