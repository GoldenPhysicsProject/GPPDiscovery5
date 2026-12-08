# Arithmetic Reeh–Schlieder: which ingredient is missing (2026-12-08)

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).

RH is NOT claimed. Status labels per GOAL.md.

## Setup
- Inside space H_in = L²(0,1). Mellin map f ↦ ∫₀¹ f(x)x^{s−1}dx is unitary onto H²(Re s > ½) (Paley–Wiener). CHECKED.
- Dilation semigroup U(θ), θ ∈ (0,1], acts as multiplication by θ^s = e^{−τ s} (τ = −log θ ≥ 0): one-sided spectrum = "positive energy". CHECKED.
- Nyman vectors ρ_θ(x) = {θ/x} − θ{1/x} have Mellin −(θ^s − θ) ζ(s)/s. They are U(θ)v − θ·v with v = {1/x}. CHECKED (classical).
- RH ⇔ span{ρ_θ} dense in H_in ⇔ ζ(s)/s has trivial inner factor on Re s > ½ ⇔ BSY integral = 0. CHECKED (Nyman 1950, Beurling 1955, Balazard–Saias–Yor 1999).

## Reeh–Schlieder needs three inputs
QFT proof (Fewster–Rejzner §5.2): (a) positive energy, (b) an INVARIANT vacuum Ω, (c) Ω cyclic for the GLOBAL algebra. Then ψ ⊥ A(O)Ω ⇒ ⟨ψ, U(τ)AΩ⟩ = ⟨ψ, U(τ)AU(−τ)Ω⟩ is a boundary value of an analytic function vanishing on an open set ⇒ ψ ⊥ global ⇒ ψ = 0.

## Audit on the arithmetic side
- (a) positive energy: holds on the inside H_in automatically. CHECKED.
- (c) global cyclicity: under the full dilation group on L²(0,∞), the integer vector has Mellin ζ(½+it)/(½+it) on the line, nonzero a.e. (zeros discrete) ⇒ cyclic (Wiener). PROVED (classical).
- (b) invariant vacuum: FAILS on the inside. The only dilation-invariant vector is x^{−1/2}, not in L². It IS a norm-1 state in the Cesàro space B² (CesaroPrincipalSeriesSelector, Lean) — but B² has two-sided spectrum, so (a) fails there.

**Finding (CHECKED reasoning, HEURISTIC as physics):** the two holograms each carry one Reeh–Schlieder ingredient. Inside = positive energy, no invariant vacuum. Outside (Cesàro) = invariant vacuum, no positive energy. The −θ·v term in ρ_θ is exactly the vacuum's non-invariance; it also cancels ζ's pole at s = 1.

**Mod-8 test bench (HEURISTIC):** for L(s, χ₋₈) (Daniel's ++−− series) there is no pole, so no −θ subtraction, yet the invariance obstruction is identical. So the pole is NOT the obstruction; vacuum invariance is.

## DEAD END (logged)
Naive transplant of Reeh–Schlieder into L²(0,1): fails at input (b). Do not retry without a genuinely invariant vacuum.

## Target (OPEN)
One space carrying BOTH positive energy and an invariant vacuum = gluing inside and outside along the fold. That is a Lax–Phillips incoming/outgoing structure (allowed route, GOAL.md). Next: write the LP gluing with outgoing = H_in, incoming = its fold image, and check whether the integer state is invariant there.

## Novelty
Hardy-space / cyclic-vector form of Nyman–Báez-Duarte is known (Noor, arXiv:1809.09577; Dixit et al. arXiv:2111.05398, 2203.05030). The Reeh–Schlieder input audit and the inside/outside split of its ingredients: not found in those; Zenodo check pending.
