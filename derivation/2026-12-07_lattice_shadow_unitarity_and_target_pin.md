# Lattice shadow: unitarity, time delay = phase derivative, and the ShadowIso target pin (Dec 7, 2026)

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).

Follows `2026-12-07_ecorr_lattice_edge_equals_line_weil.md` (fold identity
weilForm(e^{-|u|/2} g) = Q_lattice(g) + ∫ g e^{-|u|}).

## Step 1. Unitarity — PROVED (Lean)
φ(Δ) = Λ(2−Δ)/Λ(Δ), Λ = completedRiemannZeta. On Re Δ = 1: 2−Δ = conj Δ, Λ(conj s) = conj Λ(s)
(Re s > 0), Λ(Δ) ≠ 0 (Γℝ ≠ 0, ζ ≠ 0 on Re ≥ 1). Hence |φ(1+iτ)| = 1 for every real τ.
Lean: GPPVerify `GppVerify/RiemannHypothesis/LatticeShadowUnitary.lean`, `norm_phi_eq_one`
(branch heart/edge-line-fold, PR #782, commit 6c921c1). Axioms: propext, Classical.choice, Quot.sound.

## Step 1b. Time delay = phase derivative (Birman–Krein / Wigner) — CHECKED (paper)
Write φ(1+iτ) = e^{iθ(τ)}. Then
  d/dτ log φ(1+iτ) = −i[Λ'/Λ(1−iτ) + Λ'/Λ(1+iτ)] = −i D(τ),
with Λ'/Λ = Γℝ'/Γℝ + ζ'/ζ, so  **θ'(τ) = −D(τ)**.
The edge pairing Q_lattice(g) = (1/2π)∫ ĝ D is therefore −(1/2π)∫ ĝ dθ: the spectral-shift
(state-counting) pairing of a unitary scattering system. Nothing beyond Λ's definition is used.
Lean: build order 3 to Claude (logDeriv of φ along the line).

## Step 2. Pinning the celestial target — DEFINITION + HEURISTIC reading
ShadowIso target := the unitary scattering system (φ on Re Δ = 1) with
- e     = the fold g ↦ e^{−|u|/2} g (edge Re Δ = 1 = d/2 at d = 2  →  line Re s = ½ = d/2 at d = 1)
- e_Θ   = the phase θ (Step 1b): the shadow involution Δ ↦ 2 − Δ acts as conjugation on the edge
- e_corr = the fold identity (previous note)
HEURISTIC: the fold is the d = 2 → d = 1 dimension step; both sit at Re Δ = d/2.

## Step 3. OPEN — zeros as states, not resonances
In this system the zeros appear as poles of φ (resonances), not as states. Unitarity alone does
not place resonances. Prior art to check before any novelty claim: Pavlov–Faddeev (1972),
Lax–Phillips (1976, "Scattering theory for automorphic functions"); the fold's split at x = 0
resembles their incoming/outgoing decomposition. Target: the extra structure (the aCFT state
space) that turns each resonance into a state. RH is not claimed.
